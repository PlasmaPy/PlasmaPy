"""
Tests for 'validate` decorators (i.e. decorators that check objects and change them
when possible).
"""

import inspect
import re
import warnings
from typing import Any, assert_type
from unittest import mock

import astropy.units as u
import pytest
from astropy.tests.helper import assert_quantity_allclose

from plasmapy.utils.decorators.checks import CheckUnits, CheckValues
from plasmapy.utils.decorators.validators import (
    ValidateQuantities,
    _ValidationDict,
    validate_class_attributes,
    validate_quantities,
)
from plasmapy.utils.exceptions import PlasmaPyWarning


class TestValidateQuantities:
    """
    Test for decorator
    :class:`~plasmapy.utils.decorators.validators.validate_quantities` and decorator
    class :class:`~plasmapy.utils.decorators.validators.ValidateQuantities`.
    """

    unit_check_defaults = CheckUnits._CheckUnits__check_defaults  # type: Dict[str, Any]
    value_check_defaults = CheckValues._CheckValues__check_defaults  # type: Dict[str, Any]
    check_defaults = {**unit_check_defaults, **value_check_defaults}

    @staticmethod
    def foo(x):
        return x

    @staticmethod
    def foo_anno(x: u.cm):  # noqa: ANN205
        return x

    def test_inheritance(self) -> None:
        assert issubclass(ValidateQuantities, CheckUnits)
        assert issubclass(ValidateQuantities, CheckValues)

    def test_validation_dict_keys(self) -> None:
        """Test that the annotated validation options match the actual options."""
        assert _ValidationDict.__annotations__.keys() == self.check_defaults.keys()

    def test_vq_method__get_validations(self) -> None:
        # method must exist
        assert hasattr(ValidateQuantities, "validations")
        assert hasattr(ValidateQuantities, "_get_validations")

        # setup default validations
        default_validations = {
            **self.check_defaults.copy(),
            "units": [self.check_defaults["units"]],
        }

        # setup test cases
        # 'setup' = arguments for `_get_validations`
        # 'output' = expected return from `_get_validations`
        # 'raises' = if `_get_validations` raises an Exception
        # 'warns' = if `_get_validations` issues a warning

        _cases = [
            {
                "descr": "typical call...using 'can_be_negative'",
                "setup": {
                    "function": self.foo,
                    "args": (5,),
                    "kwargs": {},
                    "validations": {"x": {"units": u.cm, "can_be_negative": False}},
                },
                "output": {"x": {"units": [u.cm], "can_be_negative": False}},
            },
            {
                "descr": "typical call...using 'none_shall_pass'",
                "setup": {
                    "function": self.foo,
                    "args": (5,),
                    "kwargs": {},
                    "validations": {"x": {"units": u.cm, "none_shall_pass": True}},
                },
                "output": {"x": {"units": [u.cm], "none_shall_pass": True}},
            },
            {
                "descr": "call w/o value validations",
                "setup": {
                    "function": self.foo,
                    "args": (5,),
                    "kwargs": {},
                    "validations": {"x": {"units": u.cm}},
                },
                "output": {"x": {"units": [u.cm]}},
            },
            {
                "descr": "call w/o unit validations",
                "setup": {
                    "function": self.foo,
                    "args": (5,),
                    "kwargs": {},
                    "validations": {"x": {"can_be_inf": False}},
                },
                "raises": ValueError,
            },
            {
                "descr": "'none_shall_pass' defined w/ validations",
                "setup": {
                    "function": self.foo,
                    "args": (5,),
                    "kwargs": {},
                    "validations": {"x": {"units": [u.cm, None]}},
                },
                "output": {"x": {"units": [u.cm], "none_shall_pass": True}},
            },
            {
                "descr": "units are defined via function annotations",
                "setup": {
                    "function": self.foo_anno,
                    "args": (5,),
                    "kwargs": {},
                    "validations": {},
                },
                "output": {"x": {"units": [u.cm]}},
            },
            {
                "descr": "define 'validations_on_return",
                "setup": {
                    "function": self.foo,
                    "args": (5,),
                    "kwargs": {},
                    "validations": {"validations_on_return": {"units": [u.cm, None]}},
                },
                "output": {
                    "validations_on_return": {"units": [u.cm], "none_shall_pass": True},
                },
            },
            {
                "descr": "'none_shall_pass' is inconsistently doubly defined'",
                "setup": {
                    "function": self.foo,
                    "args": (5,),
                    "kwargs": {},
                    "validations": {
                        "x": {"units": [u.cm, None], "none_shall_pass": False},
                    },
                },
                "raises": ValueError,
            },
            {
                "descr": "define both validations on args and validations_on_return",
                "setup": {
                    "function": self.foo,
                    "args": (5,),
                    "kwargs": {},
                    "validations": {
                        "x": {"units": [u.cm], "none_shall_pass": False},
                        "validations_on_return": {
                            "units": [u.cm],
                            "can_be_zero": False,
                        },
                    },
                },
                "output": {
                    "x": {"units": [u.cm], "none_shall_pass": False},
                    "validations_on_return": {"units": [u.cm], "can_be_zero": False},
                },
            },
        ]  # type: List[Dict[str, Any]]

        for case in _cases:
            sig = inspect.signature(case["setup"]["function"])  # ty:ignore[invalid-argument-type, not-subscriptable]
            args = case["setup"]["args"]  # ty:ignore[invalid-argument-type, not-subscriptable]
            kwargs = case["setup"]["kwargs"]  # ty:ignore[invalid-argument-type, not-subscriptable]
            bound_args = sig.bind(*args, **kwargs)  # ty:ignore[invalid-argument-type, not-iterable]

            vq = ValidateQuantities(**case["setup"]["validations"])  # ty:ignore[invalid-argument-type, not-subscriptable]
            vq.f = case["setup"]["function"]  # ty:ignore[invalid-argument-type, not-subscriptable]
            if "warns" in case:
                with pytest.warns(case["warns"]):  # ty:ignore[invalid-argument-type]
                    validations = vq._get_validations(bound_args)
            elif "raises" in case:
                with pytest.raises(case["raises"]):  # ty:ignore[invalid-argument-type]
                    vq._get_validations(bound_args)
                continue
            else:
                validations = vq._get_validations(bound_args)

            # only expected argument validations exist
            assert sorted(validations.keys()) == sorted(case["output"].keys())

            # if validation key-value not specified then default is assumed
            for arg_name in case["output"]:  # ty:ignore[not-iterable]
                arg_validations = validations[arg_name]  # ty:ignore[invalid-argument-type]

                for key, val in default_validations.items():
                    if key in case["output"][arg_name]:  # ty:ignore[invalid-argument-type, not-subscriptable, unsupported-operator]
                        val = case["output"][arg_name][key]  # noqa: PLW2901  # ty:ignore[invalid-argument-type, not-subscriptable]
                    assert arg_validations[key] == val

        # method calls `_get_unit_checks` and `_get_value_checks`
        with (
            mock.patch.object(
                CheckUnits,
                "_get_unit_checks",
                return_value={},
            ) as mock_cu_get,
            mock.patch.object(
                CheckValues,
                "_get_value_checks",
                return_value={},
            ) as mock_cv_get,
        ):
            vq = ValidateQuantities(x=u.cm)
            vq.f = self.foo
            sig = inspect.signature(self.foo)
            bound_args = sig.bind(5)

            assert vq._get_validations(bound_args) == {}
            assert mock_cu_get.called
            assert mock_cv_get.called

    def test_vq_method__validate_quantity(self) -> None:
        # method must exist
        assert hasattr(ValidateQuantities, "_validate_quantity")

        # setup default validations
        default_validations = {
            **self.check_defaults.copy(),
            "units": [self.check_defaults["units"]],
        }

        # setup test cases
        # 'setup' = arguments for `_get_validations`
        # 'output' = expected return from `_get_validations`
        # 'raises' = if `_get_validations` raises an Exception
        # 'warns' = if `_get_validations` issues a warning

        _cases = [
            # typical call
            {
                "input": {
                    "args": (5 * u.cm, "arg"),
                    "validations": {**default_validations, "units": [u.cm]},
                },
                "output": 5 * u.cm,
            },
            # argument does not have units, but only one is specified
            {
                "input": {
                    "args": (5, "arg"),
                    "validations": {**default_validations, "units": [u.cm]},
                },
                "output": 5 * u.cm,
                "warns": u.UnitsWarning,
            },
            # argument does not have units and multiple unit validations specified
            {
                "input": {
                    "args": (5, "arg"),
                    "validations": {**default_validations, "units": [u.cm, u.km]},
                },
                "raises": TypeError,
            },
            # units can NOT be applied to argument
            {
                "input": {
                    "args": ({}, "arg"),
                    "validations": {**default_validations, "units": [u.cm]},
                },
                "raises": TypeError,
            },
            # argument has a standard unit conversion
            {
                "input": {
                    "args": (5.0 * u.cm, "arg"),
                    "validations": {**default_validations, "units": [u.km]},
                },
                "output": (5.0 * u.cm).to(u.km),
            },
            # return value is None and not allowed
            {
                "input": {
                    "args": (None, "validations_on_return"),
                    "validations": {
                        **default_validations,
                        "units": [u.cm],
                        "none_shall_pass": False,
                    },
                },
                "raises": ValueError,
            },
            # 'pass_equivalent_units' is True and unit conversion is not performed
            {
                "input": {
                    "args": (5 * u.cm, "arg"),
                    "validations": {
                        **default_validations,
                        "units": [u.km],
                        "pass_equivalent_units": True,
                    },
                },
                "output": 5 * u.cm,
            },
        ]

        # set up wrapped function
        vq = ValidateQuantities()
        vq.f = self.foo

        # perform tests
        for _ii, case in enumerate(_cases):
            arg, arg_name = case["input"]["args"]  # ty:ignore[not-subscriptable]
            validations = case["input"]["validations"]  # ty:ignore[not-subscriptable]

            if "warns" in case:
                with pytest.warns(case["warns"]):  # ty:ignore[invalid-argument-type]
                    _result = vq._validate_quantity(arg, arg_name, validations)  # ty:ignore[invalid-argument-type]
            elif "raises" in case:
                with pytest.raises(case["raises"]):  # ty:ignore[invalid-argument-type]
                    vq._validate_quantity(arg, arg_name, validations)  # ty:ignore[invalid-argument-type]
                continue
            else:
                _result = vq._validate_quantity(arg, arg_name, validations)  # ty:ignore[invalid-argument-type]

            assert _result == case["output"]

        # method calls `_check_unit_core` and `_check_value`
        case = {
            "input": (5.0 * u.cm, u.cm, {**default_validations, "units": [u.cm]}),
            "output": 5.0 * u.cm,
        }
        with (
            mock.patch.object(
                CheckUnits,
                "_check_unit_core",
                return_value=(5 * u.cm, u.cm, None, None),
            ) as mock_cu_checks,
            mock.patch.object(
                CheckValues,
                "_check_value",
                return_value=None,
            ) as mock_cv_checks,
        ):
            args = case["input"][:2]
            validations = case["input"][2]

            vq = ValidateQuantities(**validations)  # ty:ignore[invalid-argument-type]
            vq.f = self.foo

            assert vq._validate_quantity(*args, validations) == case["output"]  # ty:ignore[invalid-argument-type]
            assert mock_cu_checks.called
            assert mock_cv_checks.called

    def test_vq_preserves_signature(self) -> None:
        """Test `ValidateQuantities` preserves signature of wrapped function."""
        wfoo = ValidateQuantities()(self.foo_anno)
        assert hasattr(wfoo, "__signature__")
        assert wfoo.__signature__ == inspect.signature(self.foo_anno)

    def test_vq_called_as_decorator(self) -> None:
        """
        Test behavior of `ValidateQuantities.__call__` (i.e. used as a decorator).
        """
        # setup test cases
        # 'setup' = arguments for `CheckUnits` and wrapped function
        # 'output' = expected return from wrapped function
        # 'raises' = if an Exception is expected to be raised
        # 'warns' = if a warning is expected to be issued

        _cases = [
            {
                "descr": "clean execution",
                "setup": {
                    "function": self.foo,
                    "args": (2 * u.cm,),
                    "kwargs": {},
                    "validations": {"x": u.cm, "validations_on_return": u.cm},
                },
                "output": 2 * u.cm,
            },
            {
                "descr": "call with unit conversion",
                "setup": {
                    "function": self.foo,
                    "args": (2 * u.cm,),
                    "kwargs": {},
                    "validations": {"x": u.cm, "validations_on_return": u.um},
                },
                "output": (2 * u.cm).to(u.um),
            },
            {
                "descr": "argument fails checks",
                "setup": {
                    "function": self.foo,
                    "args": (2 * u.cm,),
                    "kwargs": {},
                    "validations": {"x": u.g, "validations_on_return": u.cm},
                },
                "raises": u.UnitTypeError,
            },
            {
                "descr": "return fails checks",
                "setup": {
                    "function": self.foo,
                    "args": (2 * u.cm,),
                    "kwargs": {},
                    "validations": {"x": u.cm, "validations_on_return": u.kg},
                },
                "raises": u.UnitTypeError,
            },
            {
                "descr": "decomposed units are still converted",
                "setup": {
                    "function": self.foo,
                    "args": (2 * u.kg * u.m / u.s**2,),
                    "kwargs": {},
                    "validations": {"x": u.N},
                },
                "output": (2 * u.kg * u.m / u.s**2).to(u.N),
                "extra assert": lambda x: x.unit.to_string() == u.N.to_string(),
            },
        ]

        # perform tests
        for case in _cases:
            validations = case["setup"]["validations"]  # ty:ignore[invalid-argument-type, not-subscriptable]
            func = case["setup"]["function"]  # ty:ignore[invalid-argument-type, not-subscriptable]
            wfoo = ValidateQuantities(**validations)(func)  # ty:ignore[invalid-argument-type]

            args = case["setup"]["args"]  # ty:ignore[invalid-argument-type, not-subscriptable]
            kwargs = case["setup"]["kwargs"]  # ty:ignore[invalid-argument-type, not-subscriptable]

            if "raises" in case:
                with pytest.raises(case["raises"]):  # ty:ignore[invalid-argument-type]
                    wfoo(*args, **kwargs)  # ty:ignore[invalid-argument-type, not-iterable]
                continue

            _result = wfoo(*args, **kwargs)  # ty:ignore[invalid-argument-type, not-iterable]
            assert _result == case["output"]
            if "extra assert" in case:
                assert case["extra assert"](_result)  # ty:ignore[not-callable]

        # __call__ calls methods `_get_validations` and `_validate_quantity`
        #
        # setup default validations
        default_validations = self.check_defaults.copy()
        default_validations["units"] = [default_validations.pop("units")]
        default_validations["equivalencies"] = [
            default_validations.pop("equivalencies"),
        ]
        validations: dict[str, Any] = {
            "x": {**default_validations, "units": [u.cm]},
            "validations_on_return": {**default_validations, "units": [u.cm]},
        }
        with (
            mock.patch.object(
                ValidateQuantities,
                "_get_validations",
                return_value=validations,
            ) as mock_vq_get,
            mock.patch.object(
                ValidateQuantities,
                "_validate_quantity",
                return_value=5 * u.cm,
            ) as mock_vq_validate,
        ):
            wfoo = ValidateQuantities(**validations)(self.foo)
            assert wfoo(5 * u.cm) == 5 * u.cm
            assert mock_vq_get.call_count == 1
            assert mock_vq_validate.call_count == len(validations)

        # validation 'checks_on_return' not allowed
        with pytest.raises(TypeError):
            ValidateQuantities(checks_on_return=u.cm)

        # test on class method
        class Foo:
            @ValidateQuantities()
            def __init__(self, y: u.cm) -> None:
                self.y = y

            @ValidateQuantities(validations_on_return={"can_be_negative": False})
            def bar(self, x: u.cm) -> u.m:
                return x + self.y

        foo = Foo(-10 * u.cm)
        assert foo.bar(20.0 * u.cm) == 0.1 * u.m
        with pytest.raises(ValueError):
            foo.bar(5 * u.cm)

    @mock.patch(
        f"{ValidateQuantities.__module__}.{ValidateQuantities.__qualname__}",
        side_effect=ValidateQuantities,
        autospec=True,
    )
    def test_decorator_func_def(self, mock_vq_class) -> None:
        """
        Test that :func:`~plasmapy.utils.decorators.validators.validate_quantities` is
        properly defined.
        """
        # create mock function (mock_foo) from function to mock (self.foo)
        mock_foo = mock.Mock(side_effect=self.foo, name="mock_foo", autospec=True)
        mock_foo.__name__ = "mock_foo"
        mock_foo.__signature__ = inspect.signature(self.foo)

        # setup test cases
        # 'setup' = arguments for `check_units` and wrapped function
        # 'output' = expected return from wrapped function
        # 'raises' = a raised Exception is expected
        # 'warns' = an issued warning is expected

        _cases = [
            # only argument checks
            {
                "setup": {
                    "args": (5 * u.cm,),
                    "kwargs": {},
                    "validations": {"x": u.cm},
                },
                "output": 5 * u.cm,
            },
            # argument and return checks
            {
                "setup": {
                    "args": (-3.0 * u.cm,),
                    "kwargs": {},
                    "validations": {
                        "x": {"units": u.cm, "can_be_negative": True},
                        "validations_on_return": {
                            "units": u.cm,
                            "can_be_negative": True,
                        },
                    },
                },
                "output": -3 * u.cm,
            },
        ]
        for case in _cases:
            for ii in range(2):
                # decorate
                if ii == 0:
                    # functional decorator call
                    wfoo = validate_quantities(mock_foo, **case["setup"]["validations"])  # ty:ignore[invalid-argument-type]
                elif ii == 1:
                    # sugar decorator call
                    #
                    #  @validate_quantities(x=check)
                    #      def foo(x):
                    #          return x
                    wfoo = validate_quantities(**case["setup"]["validations"])(mock_foo)  # ty:ignore[invalid-argument-type]
                else:
                    continue

                args = case["setup"]["args"]
                kwargs = case["setup"]["kwargs"]
                assert wfoo(*args, **kwargs) == case["output"]  # ty:ignore[invalid-argument-type]

                assert mock_vq_class.called
                assert mock_foo.called

                assert mock_vq_class.call_args[0] == ()
                assert sorted(mock_vq_class.call_args[1].keys()) == sorted(
                    case["setup"]["validations"].keys(),
                )

                for arg_name, validations in case["setup"]["validations"].items():
                    assert mock_vq_class.call_args[1][arg_name] == validations

                mock_vq_class.reset_mock()
                mock_foo.reset_mock()


class TestValidateClassAttributes:
    class SampleCase:  # noqa: D106
        def __init__(
            self,
            x: int | None = None,
            y: int | None = None,
            z: int | None = None,
        ) -> None:
            self.x = x
            self.y = y
            self.z = z

        @property
        @validate_class_attributes(expected_attributes=["x"])
        def require_x(self) -> int:
            return 0

        @property
        @validate_class_attributes(expected_attributes=["x", "y"])
        def require_x_and_y(self) -> int:
            return 0

        @property
        @validate_class_attributes(both_or_either_attributes=[("x", "y")])
        def require_x_or_y(self) -> int:
            return 0

        @property
        @validate_class_attributes(
            expected_attributes=["x"],
            both_or_either_attributes=[("y", "z")],
        )
        def require_x_and_either_y_or_z(self) -> int:
            return 0

        @property
        @validate_class_attributes(mutually_exclusive_attributes=[("x", "y")])
        def require_only_either_x_or_y(self) -> int:
            return 0

    @pytest.mark.parametrize(
        "test_case_constructor_keyword_arguments",
        [
            {"x": 0},
            {"y": 0},
            {"z": 0},
            {"x": 0, "y": 0},
            {"x": 0, "z": 0},
            {"y": 0, "z": 0},
        ],
    )
    def test_method_errors(self, test_case_constructor_keyword_arguments) -> None:
        """
        Test errors raised by the validate_class_attributes decorator.
        """
        test_case = self.SampleCase(**test_case_constructor_keyword_arguments)

        has_x = "x" in test_case_constructor_keyword_arguments
        has_y = "y" in test_case_constructor_keyword_arguments
        has_z = "z" in test_case_constructor_keyword_arguments

        method_return_dictionary = {
            "require_x": has_x,
            "require_x_and_y": has_x and has_y,
            "require_x_or_y": has_x or has_y,
            "require_x_and_either_y_or_z": has_x and (has_y or has_z),
            "require_only_either_x_or_y": (has_x and not has_y)
            or (has_y and not has_x),
        }

        for method, expected_to_return in method_return_dictionary.items():
            if expected_to_return:
                getattr(test_case, method)
            else:
                with pytest.raises(ValueError):
                    getattr(test_case, method)


def test_validate_quantities_argument_type_annotation() -> None:
    """
    Test that |validate_quantities| works with type annotations of
    the form ``u.Quantity[u.m]`` on a function argument.
    """

    @validate_quantities
    def f(x: u.Quantity[u.m]):  # noqa: ANN202
        return x

    argument = 100 * u.cm
    expected = 1 * u.m
    actual = f(argument)

    assert u.isclose(actual, expected)
    assert actual.unit == expected.unit


def test_validate_quantities_return_type_annotation() -> None:
    """
    Test that |validate_quantities| works with type annotations of
    the form ``u.Quantity[u.m]`` as a return argument.
    """

    @validate_quantities
    def f(x) -> u.Quantity[u.m]:
        return x

    argument = 100 * u.cm
    expected = 1 * u.m
    actual = f(argument)

    assert u.isclose(actual, expected)
    assert actual.unit == expected.unit


def test_validate_quantities_variadic_arguments() -> None:
    """
    Test that |validate_quantities| passes ``*args`` and ``**kwargs`` to
    the decorated function unchanged.
    """

    @validate_quantities
    def f(x: u.Quantity[u.m], *args, y: u.Quantity[u.s], **kwargs):  # noqa: ANN002, ANN003, ANN202
        return x, args, y, kwargs

    x, args, y, kwargs = f(300 * u.cm, 7, "a", y=2 * u.min, b=4)

    assert_quantity_allclose(x, 3 * u.m)
    assert x.unit == u.m
    assert args == (7, "a")
    assert_quantity_allclose(y, 120 * u.s)
    assert y.unit == u.s
    assert kwargs == {"b": 4}


def test_validate_quantities_variadic_arguments_omitted() -> None:
    """
    Test that |validate_quantities| does not add arguments when none are
    provided for ``*args`` and ``**kwargs``.
    """

    @validate_quantities
    def f(x: u.Quantity[u.m], *args, **kwargs):  # noqa: ANN002, ANN003, ANN202
        return x, args, kwargs

    x, args, kwargs = f(300 * u.cm)

    assert_quantity_allclose(x, 3 * u.m)
    assert args == ()
    assert kwargs == {}


def test_validate_quantities_positional_only_argument() -> None:
    """Test that |validate_quantities| works with positional-only parameters."""

    @validate_quantities
    def f(x: u.Quantity[u.m], /, y: u.Quantity[u.s]) -> u.Quantity[u.m / u.s]:
        return x / y

    actual = f(300 * u.cm, y=2 * u.s)

    assert_quantity_allclose(actual, 1.5 * u.m / u.s)
    assert actual.unit == u.m / u.s


def test_validate_quantities_method_with_variadic_arguments() -> None:
    """
    Test that |validate_quantities| passes ``self``, ``*args``, and
    ``**kwargs`` to a decorated method.
    """

    class C:
        @validate_quantities
        def f(self, x: u.Quantity[u.m], *args, **kwargs):  # noqa: ANN002, ANN003, ANN202
            return self, x, args, kwargs

    instance = C()
    self_, x, args, kwargs = instance.f(300 * u.cm, 7, b=4)

    assert self_ is instance
    assert_quantity_allclose(x, 3 * u.m)
    assert args == (7,)
    assert kwargs == {"b": 4}


def test_validate_quantities_static_types() -> None:
    """
    Test that static type checkers can find the return types of functions
    and methods decorated with |validate_quantities|.

    The calls to `~typing.assert_type` are checked by ty, and have no
    effect when the test is run.
    """

    @validate_quantities
    def without_arguments(x: u.Quantity[u.m], n: int = 2) -> int:  # noqa: ARG001
        return n

    @validate_quantities(x={"can_be_negative": False})
    def with_arguments(x: u.Quantity[u.m], name: str) -> str:  # noqa: ARG001
        return name

    class C:
        @validate_quantities
        def method(self, x: u.Quantity[u.m], n: int) -> list[int]:  # noqa: ARG002
            return [n]

    assert assert_type(without_arguments(3 * u.m), int) == 2
    assert assert_type(with_arguments(3 * u.m, name="a"), str) == "a"
    assert assert_type(C().method(3 * u.m, 5), list[int]) == [5]


def test_validate_quantities_repeated_calls() -> None:
    """
    Test that each call to a decorated function is validated, regardless
    of the arguments and outcomes of earlier calls.
    """

    @validate_quantities(x={"can_be_negative": False})
    def f(x: u.Quantity[u.m], y: u.Quantity[u.s] = None) -> u.Quantity[u.km]:
        return x if y is None else 3 * x

    assert_quantity_allclose(f(200 * u.cm), 0.002 * u.km, rtol=1e-12)

    with pytest.raises(u.UnitTypeError):
        f(200 * u.kg)

    with pytest.raises(ValueError, match="negative"):
        f(-200 * u.cm)

    with pytest.raises(u.UnitTypeError):
        f(200 * u.cm, y=5 * u.kg)

    result = f(0.5 * u.km, y=5 * u.ms)
    assert_quantity_allclose(result, 1.5 * u.km, rtol=1e-12)
    assert result.unit == u.km


def test_validate_quantities_instance_used_for_multiple_functions() -> None:
    """
    Test that functions decorated with the same `ValidateQuantities`
    instance are each validated according to their own annotations.
    """
    decorator = ValidateQuantities()

    @decorator
    def length(x: u.Quantity[u.m]) -> u.Quantity[u.m]:
        return x

    @decorator
    def duration(x: u.Quantity[u.s]) -> u.Quantity[u.s]:
        return x

    for _ in range(2):
        assert_quantity_allclose(length(200 * u.cm), 2 * u.m, rtol=1e-12)
        assert_quantity_allclose(duration(300 * u.ms), 0.3 * u.s, rtol=1e-12)

        with pytest.raises(u.UnitTypeError):
            length(5 * u.s)

        with pytest.raises(u.UnitTypeError):
            duration(5 * u.m)


def test_validate_quantities_missing_parameter_warning() -> None:
    """
    Test that validations for a parameter that does not exist cause a
    warning the first time that the decorated function is called.
    """

    @validate_quantities(missing={"can_be_negative": False})
    def f(x: u.Quantity[u.m]) -> u.Quantity[u.m]:
        return x

    with pytest.warns(PlasmaPyWarning, match="missing"):
        f(200 * u.cm)

    # Turn warnings into errors to check that the warning is not repeated.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = f(200 * u.cm)

    assert_quantity_allclose(result, 2 * u.m, rtol=1e-12)


def test_validate_quantities_none_shall_pass_on_return() -> None:
    """Test that ``none_shall_pass=True`` allows `None` to be returned."""

    @validate_quantities(
        validations_on_return={"units": u.m, "none_shall_pass": True},
    )
    def f(x: u.Quantity[u.m]) -> u.Quantity[u.m] | None:
        return x if x > 0 * u.m else None

    assert f(-200 * u.cm) is None
    assert_quantity_allclose(f(200 * u.cm), 2 * u.m, rtol=1e-12)


def test_validate_quantities_none_on_return_not_allowed() -> None:
    """Test that `None` cannot be returned when ``none_shall_pass=False``."""

    @validate_quantities(
        validations_on_return={"units": u.m, "none_shall_pass": False},
    )
    def f() -> None:
        return None

    with pytest.raises(ValueError, match=r"return value.*can not contain Nones"):
        f()


def test_validate_quantities_inconsistent_none_shall_pass_on_return() -> None:
    """
    Test that an exception is raised when ``none_shall_pass=False`` is
    inconsistent with `None` being in the units for the return value.
    """

    @validate_quantities(
        validations_on_return={"units": [u.m, None], "none_shall_pass": False},
    )
    def f() -> u.Quantity:
        return 2 * u.m

    with pytest.raises(ValueError, match="'none_shall_pass' for the return value"):
        f()


@pytest.mark.parametrize(
    ("units", "argument", "exception", "expected_message"),
    [
        pytest.param(
            u.m,
            5 * u.kg,
            u.UnitTypeError,
            "The argument 'x' to function f() should be an astropy Quantity "
            "with the following unit: m",
            id="one unit, incompatible Quantity",
        ),
        pytest.param(
            [u.m, u.s],
            5 * u.kg,
            u.UnitTypeError,
            "The argument 'x' to function f() should be an astropy Quantity "
            "with one of the following units: m, s",
            id="two units, incompatible Quantity",
        ),
        pytest.param(
            [u.m, None],
            5 * u.kg,
            u.UnitTypeError,
            "The argument 'x' to function f() should be an astropy Quantity "
            "with the following unit: m or None",
            id="one unit or None, incompatible Quantity",
        ),
        pytest.param(
            [u.m, u.s, None],
            5 * u.kg,
            u.UnitTypeError,
            "The argument 'x' to function f() should be an astropy Quantity "
            "with one of the following units: m, s or None",
            id="two units or None, incompatible Quantity",
        ),
        pytest.param(
            [u.m, u.cm],
            5 * u.km,
            u.UnitTypeError,
            "The argument 'x' to function f() should be an astropy Quantity "
            "with one of the following units: m, cm",
            id="ambiguous conversion",
        ),
        pytest.param(
            u.m,
            {"a": 5},
            TypeError,
            "The argument 'x' to function f() should be an astropy Quantity "
            "with units equivalent to one of [m]",
            id="one unit, not a number",
        ),
        pytest.param(
            [u.m, u.s],
            5,
            TypeError,
            "The argument 'x' to function f() should be an astropy Quantity "
            "with units equivalent to one of [m, s]",
            id="two units, no units on argument",
        ),
    ],
)
def test_validate_quantities_error_messages(
    units, argument, exception, expected_message
) -> None:
    """Test the error messages for arguments with invalid types or units."""

    @validate_quantities(x=units)
    def f(x):
        return x

    with pytest.raises(exception, match=f"^{re.escape(expected_message)}$"):
        f(argument)
