import astropy.units as u
import numpy as np
import pytest
from astropy.tests.helper import assert_quantity_allclose

from plasmapy.formulary.collisions.coulomb import Coulomb_logarithm
from plasmapy.formulary.collisions.dimensionless import (
    Knudsen_number,
    coupling_parameter,
)
from plasmapy.formulary.collisions.frequencies import collision_frequency
from plasmapy.formulary.collisions.lengths import impact_parameter, mean_free_path
from plasmapy.formulary.collisions.misc import (
    Bethe_stopping,
    Spitzer_resistivity,
    mobility,
)
from plasmapy.formulary.relativity import RelativisticBody
from plasmapy.particles.atomic import stopping_power
from plasmapy.particles.particle_class import Particle
from plasmapy.utils import exceptions
from plasmapy.utils.data.downloader import _api_connection_established
from plasmapy.utils.exceptions import CouplingWarning, PhysicsWarning
from tests._helpers import assert_can_handle_nparray

check_database_connection = pytest.mark.skipif(
    not _api_connection_established(),
    reason="failed to connect to data repository",
)


@check_database_connection
@pytest.mark.parametrize(
    (
        "material",
        "rho",
        "I",
        "n_e",
        "T2",
    ),
    [
        # TODO: Add more materials  # noqa: FIX002
        (
            "ALUMINUM",
            2.7 * u.g / u.cm**3,
            166 * u.eV,
            7.8 * 10**23 * u.cm**-3,
            1.0 * u.MeV,
        ),
    ],
)
def test_Bethe_stopping(material, rho, I, n_e, T2) -> None:  # noqa: E741
    """
    The NIST PSTAR and ASTAR databases should have stopping powers similar
    to those calculated by the Bethe formula beyond a material-dependent
    energy threshold.
    """
    energy_space = np.logspace(start=np.log10(T2.to(u.MeV).value), stop=2) * u.MeV
    particle = RelativisticBody(Particle("p+"), kinetic_energy=energy_space)
    Bethe_stopping_space = Bethe_stopping(I, n_e, particle.velocity, 1)
    _, NIST_stopping_space_density = stopping_power(
        Particle("p+"),
        material,
        energy_space,
        component="electronic",
    )
    NIST_stopping_space = NIST_stopping_space_density * rho

    np.testing.assert_allclose(
        Bethe_stopping_space, NIST_stopping_space, rtol=1e-5, atol=1e-8
    )


class Test_Spitzer_resistivity:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T = 11604 * u.K
        cls.n = 1e12 * u.cm**-3
        cls.particles = ("e", "p")
        cls.z_mean = 2.5 * u.dimensionless_unscaled
        cls.V = 1e4 * u.km / u.s
        cls.True1 = 1.2665402649805445e-3
        cls.True_zmean = 0.00020264644239688712

    def test_symmetry(self) -> None:
        result = Spitzer_resistivity(self.T, self.n, self.particles)
        resultRev = Spitzer_resistivity(self.T, self.n, self.particles[::-1])
        assert result == resultRev

    def test_known1(self) -> None:
        """
        Test for known value.
        """
        methodVal = Spitzer_resistivity(
            self.T,
            self.n,
            self.particles,
            z_mean=np.nan * u.dimensionless_unscaled,
            V=np.nan * u.m / u.s,
            method="classical",
        )
        testTrue = np.isclose(self.True1, methodVal.si.value, rtol=1e-1, atol=0.0)
        errStr = f"Spitzer resistivity should be {self.True1} and not {methodVal}."
        assert testTrue, errStr

    def test_fail1(self) -> None:
        """
        Tests if test_known1() would fail if we slightly adjusted the
        value comparison by some quantity close to numerical error.
        """
        fail1 = self.True1 * (1 + 1e-15)
        methodVal = Spitzer_resistivity(
            self.T,
            self.n,
            self.particles,
            z_mean=np.nan * u.dimensionless_unscaled,
            V=np.nan * u.m / u.s,
            method="classical",
        )
        testTrue = not np.isclose(methodVal.si.value, fail1, rtol=1e-16, atol=0.0)
        errStr = (
            f"Spitzer resistivity value test gives {methodVal} and "
            f"should not be equal to {fail1}."
        )
        assert testTrue, errStr

    def test_zmean(self) -> None:
        """Testing Spitzer when z_mean is passed."""
        methodVal = Spitzer_resistivity(
            self.T,
            self.n,
            self.particles,
            z_mean=self.z_mean,
            V=np.nan * u.m / u.s,
            method="classical",
        )
        testTrue = np.isclose(self.True_zmean, methodVal.si.value, rtol=1e-1, atol=0.0)
        errStr = f"Spitzer resistivity should be {self.True_zmean} and not {methodVal}."
        assert testTrue, errStr

    # TODO: vector z_mean  # noqa: FIX002
    @pytest.mark.parametrize("insert_some_nans", [[], ["V"]])
    @pytest.mark.parametrize("insert_all_nans", [[], ["V"]])
    def test_handle_nparrays(self, insert_some_nans, insert_all_nans) -> None:
        """Test for ability to handle numpy array quantities"""
        assert_can_handle_nparray(
            Spitzer_resistivity,
            insert_some_nans,
            insert_all_nans,
            {},
        )


class Test_mobility:
    @classmethod
    def setup_class(cls) -> None:
        """Initializing parameters for tests"""
        cls.T = 11604 * u.K
        cls.n_e = 1e17 * u.cm**-3
        cls.particles = ("e", "p")
        cls.z_mean = 2.5 * u.dimensionless_unscaled
        cls.V = 1e4 * u.km / u.s
        cls.True1 = 0.13066090887074902
        cls.True_zmean = 0.32665227217687254

    def test_symmetry(self) -> None:
        with pytest.warns(CouplingWarning):  # noqa: PT031
            result = mobility(self.T, self.n_e, self.particles)
            resultRev = mobility(self.T, self.n_e, self.particles[::-1])
        assert result == resultRev

    def test_known1(self) -> None:
        """
        Test for known value.
        """
        with pytest.warns(PhysicsWarning, match="strong coupling effects"):
            methodVal = mobility(
                self.T,
                self.n_e,
                self.particles,
                z_mean=np.nan * u.dimensionless_unscaled,
                V=np.nan * u.m / u.s,
                method="classical",
            )
        testTrue = np.isclose(self.True1, methodVal.si.value, rtol=1e-1, atol=0.0)
        errStr = f"Mobility should be {self.True1} and not {methodVal}."
        assert testTrue, errStr

    def test_fail1(self) -> None:
        """
        Tests if test_known1() would fail if we slightly adjusted the
        value comparison by some quantity close to numerical error.
        """
        fail1 = self.True1 * (1 + 1e-15)
        with pytest.warns(PhysicsWarning, match="strong coupling effects"):
            methodVal = mobility(
                self.T,
                self.n_e,
                self.particles,
                z_mean=np.nan * u.dimensionless_unscaled,
                V=np.nan * u.m / u.s,
                method="classical",
            )
        testTrue = not np.isclose(methodVal.si.value, fail1, rtol=1e-16, atol=0.0)
        errStr = (
            f"Mobility value test gives {methodVal} and should not be equal to {fail1}."
        )
        assert testTrue, errStr

    def test_zmean(self) -> None:
        """Testing mobility when z_mean is passed."""
        with pytest.warns(exceptions.PhysicsWarning, match="strong coupling effects"):
            methodVal = mobility(
                self.T,
                self.n_e,
                self.particles,
                z_mean=self.z_mean,
                V=np.nan * u.m / u.s,
                method="classical",
            )
        testTrue = np.isclose(self.True_zmean, methodVal.si.value, rtol=1e-1, atol=0.0)
        errStr = f"Mobility should be {self.True_zmean} and not {methodVal}."
        assert testTrue, errStr

    # TODO: vector z_mean  # noqa: FIX002
    @pytest.mark.parametrize("insert_some_nans", [[], ["V"]])
    @pytest.mark.parametrize("insert_all_nans", [[], ["V"]])
    def test_handle_nparrays(self, insert_some_nans, insert_all_nans) -> None:
        """Test for ability to handle numpy array quantities"""
        assert_can_handle_nparray(mobility, insert_some_nans, insert_all_nans, {})


_T = 1e6 * u.K
_n = 1e20 * u.m**-3
_species = ("e-", "He-4 2+")


@pytest.mark.parametrize("method", ["classical", "hls_full_interp"])
@pytest.mark.parametrize(
    "function",
    [
        lambda **kwargs: impact_parameter(_T, _n, _species, **kwargs)[1],
        lambda **kwargs: Coulomb_logarithm(_T, _n, _species, **kwargs),
        lambda **kwargs: coupling_parameter(
            _T, _n, _species, **{**kwargs, "method": "classical"}
        ),
        lambda **kwargs: collision_frequency(_T, _n, _species, **kwargs),
        lambda **kwargs: mean_free_path(_T, _n, _species, **kwargs),
        lambda **kwargs: Knudsen_number(2 * u.m, _T, _n, _species, **kwargs),
        lambda **kwargs: mobility(_T, _n, _species, **kwargs),
        lambda **kwargs: Spitzer_resistivity(_T, _n, _species, **kwargs),
    ],
    ids=[
        "impact_parameter",
        "Coulomb_logarithm",
        "coupling_parameter",
        "collision_frequency",
        "mean_free_path",
        "Knudsen_number",
        "mobility",
        "Spitzer_resistivity",
    ],
)
def test_array_of_z_mean(function, method) -> None:
    """Test that results for arrays of ``z_mean`` match results for scalars."""
    z_mean = np.array([[1.2, 1.7, 1.9], [0.5, 1.5, 2.0]])
    result = np.broadcast_to(
        function(z_mean=z_mean, method=method), z_mean.shape, subok=True
    )
    for index in np.ndindex(z_mean.shape):
        expected = function(z_mean=z_mean[index], method=method)
        assert_quantity_allclose(result[index], expected, rtol=1e-12)


@pytest.mark.parametrize(
    "function", [coupling_parameter, mobility, Spitzer_resistivity]
)
def test_array_of_z_mean_with_missing_elements(function) -> None:
    """Test that the default is used only for elements of ``z_mean`` that are NaN."""
    result = function(_T, _n, _species, z_mean=np.array([1.2, np.nan]))
    assert_quantity_allclose(
        result[0], function(_T, _n, _species, z_mean=1.2), rtol=1e-12
    )
    assert_quantity_allclose(result[1], function(_T, _n, _species), rtol=1e-12)


@pytest.mark.parametrize(
    "method", ["ls_full_interp", "hls_max_interp", "hls_full_interp"]
)
def test_required_z_mean_with_missing_elements(method) -> None:
    """Test that methods that need ``z_mean`` need every element of it."""
    with pytest.raises(ValueError, match="Must provide a z_mean"):
        impact_parameter(
            _T, _n, _species, z_mean=np.array([1.2, np.nan]), method=method
        )
