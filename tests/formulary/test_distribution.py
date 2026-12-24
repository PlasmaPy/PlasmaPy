"""Tests for functions that uses Distribution functions."""

import astropy.units as u
import numpy as np
import pytest
import scipy.integrate as spint
from astropy.constants import k_B, m_e
from astropy.tests.helper import assert_quantity_allclose

from plasmapy.formulary.distribution import (
    Maxwellian_1D,
    Maxwellian_speed_1D,
    Maxwellian_speed_2D,
    Maxwellian_speed_3D,
    Maxwellian_velocity_2D,
    Maxwellian_velocity_3D,
    kappa_velocity_1D,
    kappa_velocity_3D,
)
from plasmapy.formulary.speeds import kappa_thermal_speed, thermal_speed


class Test_Maxwellian_1D:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T_e = 30000 * u.K
        cls.v = 1e5 * u.m / u.s
        cls.v_drift = 1000000 * u.m / u.s
        cls.v_drift2 = 0 * u.m / u.s
        cls.v_drift3 = 1e5 * u.m / u.s
        cls.start = -5000
        cls.stop = -cls.start
        cls.dv = 10000 * u.m / u.s
        cls.v_vect = np.arange(cls.start, cls.stop, dtype="float64") * cls.dv
        cls.particle = "e-"
        cls.vTh = thermal_speed(cls.T_e, particle=cls.particle, method="most_probable")
        cls.distFuncTrue = 5.851627151617136e-07

    def test_max_noDrift(self) -> None:
        """
        Checks maximum value of distribution function is in expected place,
        when there is no drift applied.
        """
        max_index = Maxwellian_1D(
            self.v_vect,
            T=self.T_e,
            particle=self.particle,
            v_drift=0 * u.m / u.s,
        ).argmax()
        np.testing.assert_allclose(
            self.v_vect[max_index].value, 0.0, rtol=1e-5, atol=1e-8
        )

    def test_max_drift(self) -> None:
        """
        Checks maximum value of distribution function is in expected place,
        when there is drift applied.
        """
        max_index = Maxwellian_1D(
            self.v_vect,
            T=self.T_e,
            particle=self.particle,
            v_drift=self.v_drift,
        ).argmax()
        np.testing.assert_allclose(
            self.v_vect[max_index].value, self.v_drift.value, rtol=1e-5, atol=1e-8
        )

    def test_norm(self) -> None:
        """
        Tests whether distribution function is normalized, and integrates to 1.
        """
        # converting vTh to unitless
        vTh = self.vTh.si.value
        # setting up integration from -10*vTh to 10*vTh, which is close to Inf
        infApprox = 10 * vTh
        # integrating, this should be close to 1
        integ = spint.quad(
            Maxwellian_1D,
            -infApprox,
            infApprox,
            args=(self.T_e, self.particle, 0, vTh, "unitless"),
            epsabs=1e0,
            epsrel=1e0,
        )
        # value returned from quad is (integral, error), we just need
        # the 1st
        integVal = integ[0]
        exceptStr = f"Integral of distribution function should be 1 and not {integVal}."
        assert np.isclose(integVal, 1, rtol=1e-3, atol=0.0), exceptStr

    def test_std(self) -> None:
        """
        Tests standard deviation of function?
        """
        std = (
            Maxwellian_1D(self.v_vect, T=self.T_e, particle=self.particle)
            * self.v_vect**2
            * self.dv
        ).sum()
        std = np.sqrt(std)
        T_distri = (std**2 / k_B * m_e).to(u.K)
        np.testing.assert_allclose(T_distri.value, self.T_e.value, rtol=1e-5, atol=1e-8)

    def test_units_no_vTh(self) -> None:
        """
        Tests distribution function with units, but not passing vTh.
        """
        distFunc = Maxwellian_1D(
            v=self.v,
            T=self.T_e,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_units_vTh(self) -> None:
        """
        Tests distribution function with units and passing vTh.
        """
        distFunc = Maxwellian_1D(
            v=self.v,
            T=self.T_e,
            vTh=self.vTh,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_unitless_no_vTh(self) -> None:
        """
        Tests distribution function without units, and not passing vTh.
        """
        # converting T to SI then stripping units
        T_e = self.T_e.to(u.K, equivalencies=u.temperature_energy())
        T_e = T_e.si.value
        distFunc = Maxwellian_1D(
            v=self.v.si.value,
            T=T_e,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_unitless_vTh(self) -> None:
        """
        Tests distribution function without units, and with passing vTh.
        """
        # converting T to SI then stripping units
        T_e = self.T_e.to(u.K, equivalencies=u.temperature_energy())
        T_e = T_e.si.value
        distFunc = Maxwellian_1D(
            v=self.v.si.value,
            T=T_e,
            vTh=self.vTh.si.value,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_zero_drift_units(self) -> None:
        """
        Testing inputting drift equal to 0 with units. These should just
        get passed and not have extra units applied to them.
        """
        distFunc = Maxwellian_1D(
            v=self.v,
            T=self.T_e,
            particle=self.particle,
            v_drift=self.v_drift2,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_value_drift_units(self) -> None:
        """
        Testing vdrifts with values
        """
        testVal = ((self.vTh**2 * np.pi) ** (-1 / 2)).si.value
        distFunc = Maxwellian_1D(
            v=self.v,
            T=self.T_e,
            particle=self.particle,
            v_drift=self.v_drift3,
            units="units",
        )
        errStr = f"Distribution function should be {testVal} and not {distFunc}."
        assert np.isclose(distFunc.value, testVal, rtol=1e-5, atol=0.0), errStr

    def test_no_units(self) -> None:
        """
        Test resulting error from using incorrect units parameter
        """
        with pytest.raises(ValueError):
            Maxwellian_1D(
                v=self.v.value,
                T=self.T_e.value,
                particle=self.particle,
                v_drift=self.v_drift3.value,
                units="Lorem ipsum",
            )


class Test_Maxwellian_speed_1D:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T = 1.0 * u.eV
        cls.particle = "H+"
        # get thermal velocity and thermal velocity squared
        cls.vTh = thermal_speed(cls.T, particle=cls.particle, method="most_probable")
        cls.v = 1e5 * u.m / u.s
        cls.v_drift = 0 * u.m / u.s
        cls.v_drift2 = 1e5 * u.m / u.s
        cls.distFuncTrue = 1.72940389716217e-27
        cls.distFuncDrift = 2 * (cls.vTh**2 * np.pi) ** (-1 / 2)

    def test_norm(self) -> None:
        """
        Tests whether distribution function is normalized, and integrates to 1.
        """
        # setting up integration from 0 to 10*vTh
        xData1D = np.arange(0, 10.01, 0.01) * self.vTh
        yData1D = Maxwellian_speed_1D(v=xData1D, T=self.T, particle=self.particle)
        # integrating, this should be close to 1
        integ = spint.trapezoid(y=yData1D, x=xData1D)
        exceptStr = "Integral of distribution function should be 1."
        assert np.isclose(integ.value, 1), exceptStr

    def test_units_no_vTh(self) -> None:
        """
        Tests distribution function with units, but not passing vTh.
        """
        distFunc = Maxwellian_speed_1D(
            v=self.v,
            T=self.T,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_units_vTh(self) -> None:
        """
        Tests distribution function with units and passing vTh.
        """
        distFunc = Maxwellian_speed_1D(
            v=self.v,
            T=self.T,
            vTh=self.vTh,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_unitless_no_vTh(self) -> None:
        """
        Tests distribution function without units, and not passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_speed_1D(
            v=self.v.si.value,
            T=T,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_unitless_vTh(self) -> None:
        """
        Tests distribution function without units, and with passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_speed_1D(
            v=self.v.si.value,
            T=T,
            vTh=self.vTh.si.value,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_zero_drift_units(self) -> None:
        """
        Testing inputting drift equal to 0 with units. These should just
        get passed and not have extra units applied to them.
        """
        distFunc = Maxwellian_speed_1D(
            v=self.v,
            T=self.T,
            particle=self.particle,
            v_drift=self.v_drift,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_value_drift_units(self) -> None:
        """
        Testing vdrifts with values
        """
        distFunc = Maxwellian_speed_1D(
            v=self.v,
            T=self.T,
            particle=self.particle,
            v_drift=self.v_drift2,
            units="units",
        )
        errStr = f"Distribution function should be 0.0 and not {distFunc}."
        assert np.isclose(
            distFunc.value,
            self.distFuncDrift.value,
            rtol=1e-5,
            atol=0.0,
        ), errStr

    def test_no_units(self) -> None:
        """
        Test resulting error from using incorrect units parameter
        """
        with pytest.raises(ValueError):
            Maxwellian_speed_1D(
                v=self.v.value,
                T=self.T.value,
                particle=self.particle,
                v_drift=self.v_drift2.value,
                units="Lorem ipsum",
            )


class Test_Maxwellian_velocity_2D:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T = 1.0 * u.eV
        cls.particle = "H+"
        # get thermal velocity and thermal velocity squared
        cls.vTh = thermal_speed(cls.T, particle=cls.particle, method="most_probable")
        cls.vx = 1e5 * u.m / u.s
        cls.vy = 1e5 * u.m / u.s
        cls.vx_drift = 0 * u.m / u.s
        cls.vy_drift = 0 * u.m / u.s
        cls.vx_drift2 = 1e5 * u.m / u.s
        cls.vy_drift2 = 1e5 * u.m / u.s
        cls.distFuncTrue = 7.477094598799251e-55

    def test_norm(self) -> None:
        """
        Tests whether distribution function is normalized, and integrates to 1.
        """
        # converting vTh to unitless
        vTh = self.vTh.si.value
        # setting up integration from -10*vTh to 10*vTh, which is close to Inf
        infApprox = 10 * vTh
        # integrating, this should be close to 1
        integ = spint.dblquad(
            Maxwellian_velocity_2D,
            -infApprox,
            infApprox,
            lambda y: -infApprox,
            lambda y: infApprox,
            args=(self.T, self.particle, 0, 0, vTh, "unitless"),
            epsabs=1e0,
            epsrel=1e0,
        )
        # value returned from dblquad is (integral, error), we just need
        # the 1st
        integVal = integ[0]
        exceptStr = f"Integral of distribution function should be 1 and not {integVal}."
        assert np.isclose(integVal, 1, rtol=1e-3, atol=0.0), exceptStr

    def test_units_no_vTh(self) -> None:
        """
        Tests distribution function with units, but not passing vTh.
        """
        distFunc = Maxwellian_velocity_2D(
            vx=self.vx,
            vy=self.vy,
            T=self.T,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_units_vTh(self) -> None:
        """
        Tests distribution function with units and passing vTh.
        """
        distFunc = Maxwellian_velocity_2D(
            vx=self.vx,
            vy=self.vy,
            T=self.T,
            vTh=self.vTh,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_unitless_no_vTh(self) -> None:
        """
        Tests distribution function without units, and not passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_velocity_2D(
            vx=self.vx.si.value,
            vy=self.vy.si.value,
            T=T,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_unitless_vTh(self) -> None:
        """
        Tests distribution function without units, and with passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_velocity_2D(
            vx=self.vx.si.value,
            vy=self.vy.si.value,
            T=T,
            vTh=self.vTh.si.value,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_zero_drift_units(self) -> None:
        """
        Testing inputting drift equal to 0 with units. These should just
        get passed and not have extra units applied to them.
        """
        distFunc = Maxwellian_velocity_2D(
            vx=self.vx,
            vy=self.vy,
            T=self.T,
            particle=self.particle,
            vx_drift=self.vx_drift,
            vy_drift=self.vy_drift,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_value_drift_units(self) -> None:
        """
        Testing vdrifts with values
        """
        testVal = ((self.vTh**2 * np.pi) ** (-1)).si.value
        distFunc = Maxwellian_velocity_2D(
            vx=self.vx,
            vy=self.vy,
            T=self.T,
            particle=self.particle,
            vx_drift=self.vx_drift2,
            vy_drift=self.vy_drift2,
            units="units",
        )
        errStr = f"Distribution function should be {testVal} and not {distFunc}."
        assert np.isclose(distFunc.value, testVal, rtol=1e-5, atol=0.0), errStr

    def test_no_units(self) -> None:
        """
        Test resulting error from using incorrect units parameter
        """
        with pytest.raises(ValueError):
            Maxwellian_velocity_2D(
                vx=self.vx.value,
                vy=self.vy.value,
                T=self.T.value,
                particle=self.particle,
                vx_drift=self.vx_drift.value,
                vy_drift=self.vy_drift.value,
                units="Lorem ipsum",
            )


@pytest.mark.slow
class Test_Maxwellian_speed_2D:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T = 1.0 * u.eV
        cls.particle = "H+"
        # get thermal velocity and thermal velocity squared
        cls.vTh = thermal_speed(cls.T, particle=cls.particle, method="most_probable")
        cls.v = 1e5 * u.m / u.s
        cls.v_drift = 0 * u.m / u.s
        cls.v_drift2 = 1e5 * u.m / u.s
        cls.distFuncTrue = 2.2148166449365907e-26

    def test_norm(self) -> None:
        """
        Tests whether distribution function is normalized, and integrates to 1.
        """
        # setting up integration from 0 to 10*vTh
        xData1D = np.arange(0, 10.001, 0.001) * self.vTh
        yData1D = Maxwellian_speed_2D(v=xData1D, T=self.T, particle=self.particle)
        # integrating, this should be close to 1
        integ = spint.trapezoid(y=yData1D, x=xData1D)
        exceptStr = "Integral of distribution function should be 1."
        assert np.isclose(integ.value, 1), exceptStr

    def test_units_no_vTh(self) -> None:
        """
        Tests distribution function with units, but not passing vTh.
        """
        distFunc = Maxwellian_speed_2D(
            v=self.v,
            T=self.T,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_units_vTh(self) -> None:
        """
        Tests distribution function with units and passing vTh.
        """
        distFunc = Maxwellian_speed_2D(
            v=self.v,
            T=self.T,
            vTh=self.vTh,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_unitless_no_vTh(self) -> None:
        """
        Tests distribution function without units, and not passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_speed_2D(
            v=self.v.si.value,
            T=T,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_unitless_vTh(self) -> None:
        """
        Tests distribution function without units, and with passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_speed_2D(
            v=self.v.si.value,
            T=T,
            vTh=self.vTh.si.value,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_zero_drift_units(self) -> None:
        """
        Testing inputting drift equal to 0 with units. These should just
        get passed and not have extra units applied to them.
        """
        distFunc = Maxwellian_speed_2D(
            v=self.v,
            T=self.T,
            particle=self.particle,
            v_drift=self.v_drift,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_value_drift_units(self) -> None:
        """
        Testing vdrifts with values
        """
        with pytest.raises(NotImplementedError):
            Maxwellian_speed_2D(
                v=self.v,
                T=self.T,
                particle=self.particle,
                v_drift=self.v_drift2,
                units="units",
            )

    def test_no_units(self) -> None:
        """
        Test resulting error from using incorrect units parameter
        """
        with pytest.raises(ValueError):
            Maxwellian_speed_2D(
                v=self.v.value,
                T=self.T.value,
                particle=self.particle,
                v_drift=self.v_drift.value,
                units="Lorem ipsum",
            )


class Test_Maxwellian_velocity_3D:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T = 1.0 * u.eV
        cls.particle = "H+"
        # get thermal velocity and thermal velocity squared
        cls.vTh = thermal_speed(cls.T, particle=cls.particle, method="most_probable")
        cls.vx = 1e5 * u.m / u.s
        cls.vy = 1e5 * u.m / u.s
        cls.vz = 1e5 * u.m / u.s
        cls.vx_drift = 0 * u.m / u.s
        cls.vy_drift = 0 * u.m / u.s
        cls.vz_drift = 0 * u.m / u.s
        cls.vx_drift2 = 1e5 * u.m / u.s
        cls.vy_drift2 = 1e5 * u.m / u.s
        cls.vz_drift2 = 1e5 * u.m / u.s
        cls.distFuncTrue = 6.465458269306909e-82

    @pytest.mark.skip(
        reason=(
            "This test is extremely slow because of the 3D integral, so "
            "it should only be run when updating distribution.py."
        ),
    )
    def test_norm(self) -> None:
        """
        Tests whether distribution function is normalized, and integrates to 1.
        """
        # converting vTh to unitless
        vTh = self.vTh.si.value
        # setting up integration from -10*vTh to 10*vTh, which is close to Inf
        infApprox = 10 * vTh
        # integrating, this should be close to 1
        integ = spint.tplquad(
            Maxwellian_velocity_3D,
            -infApprox,
            infApprox,
            lambda z: -infApprox,
            lambda z: infApprox,
            lambda z, y: -infApprox,
            lambda z, y: infApprox,
            args=(self.T, self.particle, 0, 0, 0, vTh, "unitless"),
            epsabs=1e0,
            epsrel=1e0,
        )
        # value returned from tplquad is (integral, error), we just need
        # the 1st
        integVal = integ[0]
        exceptStr = f"Integral of distribution function should be 1 and not {integVal}."
        assert np.isclose(integVal, 1, rtol=1e-3, atol=0.0), exceptStr

    def test_units_no_vTh(self) -> None:
        """
        Tests distribution function with units, but not passing vTh.
        """
        distFunc = Maxwellian_velocity_3D(
            vx=self.vx,
            vy=self.vy,
            vz=self.vz,
            T=self.T,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_units_vTh(self) -> None:
        """
        Tests distribution function with units and passing vTh.
        """
        distFunc = Maxwellian_velocity_3D(
            vx=self.vx,
            vy=self.vy,
            vz=self.vz,
            T=self.T,
            vTh=self.vTh,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_unitless_no_vTh(self) -> None:
        """
        Tests distribution function without units, and not passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_velocity_3D(
            vx=self.vx.si.value,
            vy=self.vy.si.value,
            vz=self.vz.si.value,
            T=T,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_unitless_vTh(self) -> None:
        """
        Tests distribution function without units, and with passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_velocity_3D(
            vx=self.vx.si.value,
            vy=self.vy.si.value,
            vz=self.vz.si.value,
            T=T,
            vTh=self.vTh.si.value,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_zero_drift_units(self) -> None:
        """
        Testing inputting drift equal to 0 with units. These should just
        get passed and not have extra units applied to them.
        """
        distFunc = Maxwellian_velocity_3D(
            vx=self.vx,
            vy=self.vy,
            vz=self.vz,
            T=self.T,
            particle=self.particle,
            vx_drift=self.vx_drift,
            vy_drift=self.vy_drift,
            vz_drift=self.vz_drift,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_value_drift_units(self) -> None:
        """
        Testing vdrifts with values
        """
        testVal = ((self.vTh**2 * np.pi) ** (-3 / 2)).si.value
        distFunc = Maxwellian_velocity_3D(
            vx=self.vx,
            vy=self.vy,
            vz=self.vz,
            T=self.T,
            particle=self.particle,
            vx_drift=self.vx_drift2,
            vy_drift=self.vy_drift2,
            vz_drift=self.vz_drift2,
            units="units",
        )
        errStr = f"Distribution function should be {testVal} and not {distFunc}."
        assert np.isclose(distFunc.value, testVal, rtol=1e-5, atol=0.0), errStr

    def test_no_units(self) -> None:
        """
        Test resulting error from using incorrect units parameter
        """
        with pytest.raises(ValueError):
            Maxwellian_velocity_3D(
                vx=self.vx.value,
                vy=self.vy.value,
                vz=self.vz.value,
                T=self.T.value,
                particle=self.particle,
                vx_drift=self.vx_drift2.value,
                vy_drift=self.vy_drift2.value,
                vz_drift=self.vz_drift2.value,
                units="Lorem ipsum",
            )


class Test_Maxwellian_speed_3D:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T = 1.0 * u.eV
        cls.particle = "H+"
        # get thermal velocity and thermal velocity squared
        cls.vTh = thermal_speed(cls.T, particle=cls.particle, method="most_probable")
        cls.v = 1e5 * u.m / u.s
        cls.v_drift = 0 * u.m / u.s
        cls.v_drift2 = 1e5 * u.m / u.s
        cls.distFuncTrue = 1.8057567503860518e-25

    def test_norm(self) -> None:
        """
        Tests whether distribution function is normalized, and integrates to 1.
        """
        # setting up integration from 0 to 10*vTh
        xData1D = np.arange(0, 10.01, 0.01) * self.vTh
        yData1D = Maxwellian_speed_3D(v=xData1D, T=self.T, particle=self.particle)
        # integrating, this should be close to 1
        integ = spint.trapezoid(y=yData1D, x=xData1D)
        exceptStr = "Integral of distribution function should be 1."
        assert np.isclose(integ.value, 1), exceptStr

    def test_units_no_vTh(self) -> None:
        """
        Tests distribution function with units, but not passing vTh.
        """
        distFunc = Maxwellian_speed_3D(
            v=self.v,
            T=self.T,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_units_vTh(self) -> None:
        """
        Tests distribution function with units and passing vTh.
        """
        distFunc = Maxwellian_speed_3D(
            v=self.v,
            T=self.T,
            vTh=self.vTh,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_unitless_no_vTh(self) -> None:
        """
        Tests distribution function without units, and not passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_speed_3D(
            v=self.v.si.value,
            T=T,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_unitless_vTh(self) -> None:
        """
        Tests distribution function without units, and with passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = Maxwellian_speed_3D(
            v=self.v.si.value,
            T=T,
            vTh=self.vTh.si.value,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_zero_drift_units(self) -> None:
        """
        Testing inputting drift equal to 0 with units. These should just
        get passed and not have extra units applied to them.
        """
        distFunc = Maxwellian_speed_3D(
            v=self.v,
            T=self.T,
            particle=self.particle,
            v_drift=self.v_drift,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_value_drift_units(self) -> None:
        """
        Testing vdrifts with values
        """
        with pytest.raises(NotImplementedError):
            Maxwellian_speed_3D(
                v=self.v,
                T=self.T,
                particle=self.particle,
                v_drift=self.v_drift2,
                units="units",
            )

    def test_no_units(self) -> None:
        """
        Test resulting error from using incorrect units parameter
        """
        with pytest.raises(ValueError):
            Maxwellian_speed_3D(
                v=self.v.value,
                T=self.T.value,
                particle=self.particle,
                v_drift=self.v_drift.value,
                units="Lorem ipsum",
            )


class Test_kappa_velocity_1D:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T_e = 30000 * u.K
        cls.kappa = 4
        cls.kappaInvalid = 3 / 2
        cls.v = 1e5 * u.m / u.s
        cls.v_drift = 1000000 * u.m / u.s
        cls.v_drift2 = 0 * u.m / u.s
        cls.v_drift3 = 1e5 * u.m / u.s
        cls.start = -5000
        cls.stop = -cls.start
        cls.dv = 10000 * u.m / u.s
        cls.v_vect = np.arange(cls.start, cls.stop, dtype="float64") * cls.dv
        cls.particle = "e-"
        cls.vTh = kappa_thermal_speed(cls.T_e, kappa=cls.kappa, particle=cls.particle)
        cls.distFuncTrue = 6.637935187755855e-07

    def test_invalid_kappa(self) -> None:
        """
        Checks if function raises error when kappa <= 3/2 is passed as an
        argument.
        """
        with pytest.raises(ValueError):
            kappa_velocity_1D(
                v=self.v,
                T=self.T_e,
                kappa=self.kappaInvalid,
                particle=self.particle,
                units="units",
            )

    def test_max_noDrift(self) -> None:
        """
        Checks maximum value of distribution function is in expected place,
        when there is no drift applied.
        """
        max_index = kappa_velocity_1D(
            self.v_vect,
            T=self.T_e,
            kappa=self.kappa,
            particle=self.particle,
            v_drift=0 * u.m / u.s,
        ).argmax()
        np.testing.assert_allclose(
            self.v_vect[max_index].value, 0.0, rtol=1e-5, atol=1e-8
        )

    def test_max_drift(self) -> None:
        """
        Checks maximum value of distribution function is in expected place,
        when there is drift applied.
        """
        max_index = kappa_velocity_1D(
            self.v_vect,
            T=self.T_e,
            kappa=self.kappa,
            particle=self.particle,
            v_drift=self.v_drift,
        ).argmax()
        np.testing.assert_allclose(
            self.v_vect[max_index].value, self.v_drift.value, rtol=1e-5, atol=1e-8
        )

    def test_norm(self) -> None:
        """
        Tests whether distribution function is normalized, and integrates to 1.
        """
        # converting vTh to unitless
        vTh = self.vTh.si.value
        # setting up integration from -10*vTh to 10*vTh, which is close to Inf
        infApprox = 10 * vTh
        # integrating, this should be close to 1
        integ = spint.quad(
            kappa_velocity_1D,
            -infApprox,
            infApprox,
            args=(self.T_e, self.kappa, self.particle, 0, vTh, "unitless"),
            epsabs=1e0,
            epsrel=1e0,
        )
        # value returned from quad is (integral, error), we just need
        # the 1st
        integVal = integ[0]
        exceptStr = f"Integral of distribution function should be 1 and not {integVal}."
        assert np.isclose(integVal, 1, rtol=1e-3, atol=0.0), exceptStr

    def test_std(self) -> None:
        """
        Tests standard deviation of function?
        """
        std = (
            kappa_velocity_1D(
                self.v_vect,
                T=self.T_e,
                kappa=self.kappa,
                particle=self.particle,
            )
            * self.v_vect**2
            * self.dv
        ).sum()
        std = np.sqrt(std)
        T_distri = (std**2 / k_B * m_e).to(u.K)
        np.testing.assert_allclose(T_distri.value, self.T_e.value, rtol=1e-5, atol=1e-8)

    def test_units_no_vTh(self) -> None:
        """
        Tests distribution function with units, but not passing vTh.
        """
        distFunc = kappa_velocity_1D(
            v=self.v,
            T=self.T_e,
            kappa=self.kappa,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_units_vTh(self) -> None:
        """
        Tests distribution function with units and passing vTh.
        """
        distFunc = kappa_velocity_1D(
            v=self.v,
            T=self.T_e,
            kappa=self.kappa,
            vTh=self.vTh,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_unitless_no_vTh(self) -> None:
        """
        Tests distribution function without units, and not passing vTh.
        """
        # converting T to SI then stripping units
        T_e = self.T_e.to(u.K, equivalencies=u.temperature_energy())
        T_e = T_e.si.value
        distFunc = kappa_velocity_1D(
            v=self.v.si.value,
            T=T_e,
            kappa=self.kappa,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_unitless_vTh(self) -> None:
        """
        Tests distribution function without units, and with passing vTh.
        """
        # converting T to SI then stripping units
        T_e = self.T_e.to(u.K, equivalencies=u.temperature_energy())
        T_e = T_e.si.value
        distFunc = kappa_velocity_1D(
            v=self.v.si.value,
            T=T_e,
            kappa=self.kappa,
            vTh=self.vTh.si.value,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_zero_drift_units(self) -> None:
        """
        Testing inputting drift equal to 0 with units. These should just
        get passed and not have extra units applied to them.
        """
        distFunc = kappa_velocity_1D(
            v=self.v,
            T=self.T_e,
            kappa=self.kappa,
            particle=self.particle,
            v_drift=self.v_drift2,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_value_drift_units(self) -> None:
        """
        Testing vdrifts with values
        """
        testVal = 6.755498543630533e-07
        distFunc = kappa_velocity_1D(
            v=self.v,
            T=self.T_e,
            kappa=self.kappa,
            particle=self.particle,
            v_drift=self.v_drift3,
            units="units",
        )
        errStr = f"Distribution function should be {testVal} and not {distFunc}."
        assert np.isclose(distFunc.value, testVal, rtol=1e-5, atol=0.0), errStr

    def test_no_units(self) -> None:
        """
        Test resulting error from using incorrect units parameter
        """
        with pytest.raises(ValueError):
            kappa_velocity_1D(
                v=self.v.value,
                T=self.T_e.value,
                kappa=self.kappa,
                particle=self.particle,
                v_drift=self.v_drift3.value,
                units="Lorem ipsum",
            )


@pytest.mark.slow
class Test_kappa_velocity_3D:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T = 1.0 * u.eV
        cls.kappa = 4
        cls.kappaInvalid = 3 / 2
        cls.particle = "H+"
        # get thermal velocity and thermal velocity squared
        cls.vTh = kappa_thermal_speed(cls.T, kappa=cls.kappa, particle=cls.particle)
        cls.vx = 1e5 * u.m / u.s
        cls.vy = 1e5 * u.m / u.s
        cls.vz = 1e5 * u.m / u.s
        cls.vx_drift = 0 * u.m / u.s
        cls.vy_drift = 0 * u.m / u.s
        cls.vz_drift = 0 * u.m / u.s
        cls.vx_drift2 = 1e5 * u.m / u.s
        cls.vy_drift2 = 1e5 * u.m / u.s
        cls.vz_drift2 = 1e5 * u.m / u.s
        cls.distFuncTrue = 1.1847914288918793e-22

    def test_invalid_kappa(self) -> None:
        """
        Checks if function raises error when kappa <= 3/2 is passed as an
        argument.
        """
        with pytest.raises(ValueError):
            kappa_velocity_3D(
                vx=self.vx,
                vy=self.vy,
                vz=self.vz,
                T=self.T,
                kappa=self.kappaInvalid,
                particle=self.particle,
                units="units",
            )

    #    def test_maxwellian_limit(self):
    #        """
    #        Tests the limit of large kappa to see if kappa distribution function
    #        converges to Maxwellian.
    #        """
    #        kappaLarge = 100
    #        kappaDistFunc = kappa_velocity_3D(vx=self.vx,
    #                                          vy=self.vy,
    #                                          vz=self.vz,
    #                                          T=self.T,
    #                                          kappa=kappaLarge,
    #                                          particle=self.particle,
    #                                          vx_drift=self.vx_drift2,
    #                                          vy_drift=self.vy_drift2,
    #                                          vz_drift=self.vz_drift2,
    #                                          units="units")
    #        Teff =  self.T
    #        maxwellDistFunc = Maxwellian_velocity_3D(vx=self.vx,
    #                                                 vy=self.vy,
    #                                                 vz=self.vz,
    #                                                 T=Teff,
    #                                                 particle=self.particle,
    #                                                 vx_drift=self.vx_drift2,
    #                                                 vy_drift=self.vy_drift2,
    #                                                 vz_drift=self.vz_drift2,
    #                                                 units="units")
    #        errStr = (f"Distribution function should be {maxwellDistFunc} "
    #                  f"and not {kappaDistFunc}.")
    #        assert np.isclose(kappaDistFunc.value,
    #                          maxwellDistFunc.value,
    #                          rtol=1e-5,
    #                          atol=0.0), errStr
    #
    #        return

    @pytest.mark.skip(
        reason=(
            "This test is extremely slow because of the 3D integral, so "
            "it should only be run when updating distribution.py."
        ),
    )
    def test_norm(self) -> None:
        """
        Tests whether distribution function is normalized, and integrates to 1.
        """
        # converting vTh to unitless
        vTh = self.vTh.si.value
        # setting up integration from -10*vTh to 10*vTh, which is close to Inf
        infApprox = 10 * vTh
        # integrating, this should be close to 1
        integ = spint.tplquad(
            kappa_velocity_3D,
            -infApprox,
            infApprox,
            lambda z: -infApprox,
            lambda z: infApprox,
            lambda z, y: -infApprox,
            lambda z, y: infApprox,
            args=(self.T, self.kappa, self.particle, 0, 0, 0, vTh, "unitless"),
            epsabs=1e0,
            epsrel=1e0,
        )
        # value returned from tplquad is (integral, error), we just need
        # the 1st
        integVal = integ[0]
        exceptStr = f"Integral of distribution function should be 1 and not {integVal}."
        assert np.isclose(integVal, 1, rtol=1e-3, atol=0.0), exceptStr

    def test_units_no_vTh(self) -> None:
        """
        Tests distribution function with units, but not passing vTh.
        """
        distFunc = kappa_velocity_3D(
            vx=self.vx,
            vy=self.vy,
            vz=self.vz,
            T=self.T,
            kappa=self.kappa,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_units_vTh(self) -> None:
        """
        Tests distribution function with units and passing vTh.
        """
        distFunc = kappa_velocity_3D(
            vx=self.vx,
            vy=self.vy,
            vz=self.vz,
            T=self.T,
            kappa=self.kappa,
            vTh=self.vTh,
            particle=self.particle,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_unitless_no_vTh(self) -> None:
        """
        Tests distribution function without units, and not passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = kappa_velocity_3D(
            vx=self.vx.si.value,
            vy=self.vy.si.value,
            vz=self.vz.si.value,
            T=T,
            kappa=self.kappa,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_unitless_vTh(self) -> None:
        """
        Tests distribution function without units, and with passing vTh.
        """
        # converting T to SI then stripping units
        T = self.T.to(u.K, equivalencies=u.temperature_energy())
        T = T.si.value
        distFunc = kappa_velocity_3D(
            vx=self.vx.si.value,
            vy=self.vy.si.value,
            vz=self.vz.si.value,
            T=T,
            kappa=self.kappa,
            vTh=self.vTh.si.value,
            particle=self.particle,
            units="unitless",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc, self.distFuncTrue, rtol=1e-5, atol=0.0), errStr

    def test_zero_drift_units(self) -> None:
        """
        Testing inputting drift equal to 0 with units. These should just
        get passed and not have extra units applied to them.
        """
        distFunc = kappa_velocity_3D(
            vx=self.vx,
            vy=self.vy,
            vz=self.vz,
            T=self.T,
            kappa=self.kappa,
            particle=self.particle,
            vx_drift=self.vx_drift,
            vy_drift=self.vy_drift,
            vz_drift=self.vz_drift,
            units="units",
        )
        errStr = (
            f"Distribution function should be {self.distFuncTrue} and not {distFunc}."
        )
        assert np.isclose(distFunc.value, self.distFuncTrue, rtol=1e-5, atol=0.0), (
            errStr
        )

    def test_value_drift_units(self) -> None:
        """
        Testing vdrifts with values
        """
        testVal = 1.2376545373917465e-13
        distFunc = kappa_velocity_3D(
            vx=self.vx,
            vy=self.vy,
            vz=self.vz,
            T=self.T,
            kappa=self.kappa,
            particle=self.particle,
            vx_drift=self.vx_drift2,
            vy_drift=self.vy_drift2,
            vz_drift=self.vz_drift2,
            units="units",
        )
        errStr = f"Distribution function should be {testVal} and not {distFunc}."
        assert np.isclose(distFunc.value, testVal, rtol=1e-5, atol=0.0), errStr

    def test_no_units(self) -> None:
        """
        Test resulting error from using incorrect units parameter
        """
        with pytest.raises(ValueError):
            kappa_velocity_3D(
                vx=self.vx.value,
                vy=self.vy.value,
                vz=self.vz.value,
                T=self.T.value,
                kappa=self.kappa,
                particle=self.particle,
                vx_drift=self.vx_drift2.value,
                vy_drift=self.vy_drift2.value,
                vz_drift=self.vz_drift2.value,
                units="Lorem ipsum",
            )


# The values of kappa bracket the switch to scipy.special.poch for the
# normalization (kappa > 170) and to log1p for the power-law factor
# (kappa > 1000), and extend far beyond where scipy.special.gamma overflows.
_LARGE_KAPPAS = [170, 171, 1000, 1001, 1e6, 1e9, 1e12]


def _large_kappa_rtol(kappa: float) -> float:
    # The expansions in the tests below neglect terms of order 1 / kappa**2,
    # whose coefficients are at most about 720 for |v| <= 3 v_th; the 1e-13
    # term allows for roundoff, which is a few times 1e-15.
    return 1e3 / kappa**2 + 1e-13


@pytest.mark.parametrize("kappa", _LARGE_KAPPAS)
def test_kappa_velocity_1D_large_kappa(kappa: float) -> None:
    r"""
    Test that `kappa_velocity_1D` approaches `Maxwellian_1D` as
    :math:`κ → ∞`, including the correction of order :math:`1/κ`.

    With :math:`s = v^2 / v_{th}^2` and :math:`v_{th} = \sqrt{2 k_B T / m}`,
    ``kappa_velocity_1D`` uses :math:`κ θ^2 = (κ - 3/2) v_{th}^2`. Using
    :math:`Γ(κ + 1) / Γ(κ - 1/2) ≈ κ^{3/2} (1 - 3 / (8 κ))` and expanding
    the power-law factor gives
    :math:`f_κ / f_M ≈ 1 + (3/8 - 3 s / 2 + s^2 / 2) / κ`.
    """
    T = 1e6 * u.K
    v_th = thermal_speed(T, "e-")
    s = np.array([0, 0.01, 0.25, 1, 4, 9])
    v = np.sqrt(s) * v_th
    expected = Maxwellian_1D(v, T=T, particle="e-") * (
        1 + (3 / 8 - 3 * s / 2 + s**2 / 2) / kappa
    )
    actual = kappa_velocity_1D(v, T=T, kappa=kappa, particle="e-")
    assert_quantity_allclose(actual, expected, rtol=_large_kappa_rtol(kappa))


@pytest.mark.parametrize("kappa", _LARGE_KAPPAS)
def test_kappa_velocity_3D_large_kappa(kappa: float) -> None:
    r"""
    Test that `kappa_velocity_3D` approaches `Maxwellian_velocity_3D` as
    :math:`κ → ∞`, including the correction of order :math:`1/κ`.

    With :math:`s = |\mathbf{v}|^2 / v_{th}^2`, the same expansion as for
    the 1D case gives
    :math:`f_κ / f_M ≈ 1 + (15/8 - 5 s / 2 + s^2 / 2) / κ`.
    """
    T = 1e6 * u.K
    v_th = thermal_speed(T, "e-")
    x = np.array([0, 0.1, 0.5, 1, 2, 2.5])
    vx, vy, vz = x * v_th, 0.5 * x * v_th, -x * v_th / 3
    s = x**2 * (1 + 1 / 4 + 1 / 9)
    expected = Maxwellian_velocity_3D(vx, vy, vz, T=T, particle="e-") * (
        1 + (15 / 8 - 5 * s / 2 + s**2 / 2) / kappa
    )
    actual = kappa_velocity_3D(vx, vy, vz, T=T, kappa=kappa, particle="e-")
    assert_quantity_allclose(actual, expected, rtol=_large_kappa_rtol(kappa))


_SPEEDS = [2e5, 5e5] * u.m / u.s


@pytest.mark.parametrize("units", ["units", "unitless"])
@pytest.mark.parametrize(
    ("distribution", "ndim", "kwargs"),
    [
        (Maxwellian_1D, 1, {}),
        (Maxwellian_velocity_2D, 2, {}),
        (Maxwellian_velocity_3D, 3, {}),
        (Maxwellian_speed_1D, 1, {}),
        (Maxwellian_speed_2D, 1, {}),
        (Maxwellian_speed_3D, 1, {}),
        (kappa_velocity_1D, 1, {"kappa": 4}),
        (kappa_velocity_3D, 3, {"kappa": 4}),
    ],
)
def test_array_of_thermal_speeds(distribution, ndim, kwargs, units) -> None:
    """Test that providing thermal speeds matches providing temperatures."""
    T = [2e4, 3e4] * u.K
    if "kappa" in kwargs:
        vTh = kappa_thermal_speed(T, kwargs["kappa"], "e-")
    else:
        vTh = thermal_speed(T, "e-")
    v = _SPEEDS
    if units == "unitless":
        v, T, vTh = v.value, T.value, vTh.value
    args = [v] * ndim
    result = distribution(*args, T=T, particle="e-", vTh=vTh, units=units, **kwargs)
    expected = distribution(*args, T=T, particle="e-", units=units, **kwargs)
    assert_quantity_allclose(result, expected, rtol=1e-12)


@pytest.mark.parametrize("distribution", [Maxwellian_speed_2D, Maxwellian_speed_3D])
def test_array_of_drift_speeds(distribution) -> None:
    """Test that drift speeds may be an array only if every element is zero."""
    kwargs = {"v": _SPEEDS, "T": 3e4 * u.K, "particle": "e-"}
    result = distribution(**kwargs, v_drift=[0, 0] * u.m / u.s)
    assert_quantity_allclose(result, distribution(**kwargs), rtol=1e-12)
    with pytest.raises(NotImplementedError):
        distribution(**kwargs, v_drift=[0, 10] * u.m / u.s)


_KAPPAS = np.array([1.6, 4, 170, 171, 1000, 1001, 1e6])


@pytest.mark.parametrize("kappa_unit", [1, u.dimensionless_unscaled])
@pytest.mark.parametrize(
    ("distribution", "ndim"), [(kappa_velocity_1D, 1), (kappa_velocity_3D, 3)]
)
def test_array_of_kappa(distribution, ndim, kappa_unit) -> None:
    """Test arrays of ``kappa`` that span each of the ranges handled separately."""
    args = [2e5 * u.m / u.s] * ndim
    kwargs = {"T": 3e4 * u.K, "particle": "e-"}
    result = distribution(*args, kappa=_KAPPAS * kappa_unit, **kwargs)
    expected = [distribution(*args, kappa=kappa, **kwargs) for kappa in _KAPPAS]
    assert_quantity_allclose(result, u.Quantity(expected), rtol=1e-12)


@pytest.mark.parametrize(
    ("distribution", "ndim"), [(kappa_velocity_1D, 1), (kappa_velocity_3D, 3)]
)
def test_kappa_broadcasts_with_velocity(distribution, ndim) -> None:
    """Test a column of ``kappa`` values with a row of velocities."""
    kwargs = {"T": 3e4 * u.K, "particle": "e-"}
    kappa = np.array([2, 4, 2000])
    result = distribution(*[_SPEEDS] * ndim, kappa=kappa[:, np.newaxis], **kwargs)
    expected = [distribution(*[_SPEEDS] * ndim, kappa=k, **kwargs) for k in kappa]
    assert_quantity_allclose(result, u.Quantity(expected), rtol=1e-12)


@pytest.mark.parametrize(
    ("distribution", "ndim"), [(kappa_velocity_1D, 1), (kappa_velocity_3D, 3)]
)
def test_array_with_invalid_kappa(distribution, ndim) -> None:
    """Test that every element of ``kappa`` must be greater than 3/2."""
    args = [_SPEEDS] * ndim
    with pytest.raises(ValueError, match="> 3/2"):
        distribution(*args, T=3e4 * u.K, kappa=np.array([4, 1.5]), particle="e-")
